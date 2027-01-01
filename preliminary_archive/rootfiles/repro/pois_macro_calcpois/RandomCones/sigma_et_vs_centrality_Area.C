#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_et_vs_centrality_Area()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:24:40 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,800);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16.06,-1.14375,85.14,6.48125);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.05);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_area_basic_fx1027[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_area_basic_fy1027[9] = { 5.795156, 5.462688, 4.887656, 4.056227, 3.289817, 2.563622, 1.998044, 1.56113, 1.278485 };
   Double_t g_area_basic_fex1027[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_area_basic_fey1027[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   TGraphErrors *gre = new TGraphErrors(9,g_area_basic_fx1027,g_area_basic_fy1027,g_area_basic_fex1027,g_area_basic_fey1027);
   gre->SetName("g_area_basic");
   gre->SetTitle("Graph");

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_area_basic1027 = new TH1F("Graph_g_area_basic1027","Graph",100,0,88);
   Graph_g_area_basic1027->SetMinimum(0);
   Graph_g_area_basic1027->SetMaximum(6.1);
   Graph_g_area_basic1027->SetDirectory(nullptr);
   Graph_g_area_basic1027->SetStats(0);
   Graph_g_area_basic1027->SetLineWidth(2);
   Graph_g_area_basic1027->SetMarkerStyle(20);
   Graph_g_area_basic1027->SetMarkerSize(1.2);
   Graph_g_area_basic1027->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_area_basic1027->GetXaxis()->SetRange(0,91);
   Graph_g_area_basic1027->GetXaxis()->SetLabelFont(42);
   Graph_g_area_basic1027->GetXaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1027->GetXaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1027->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_area_basic1027->GetXaxis()->SetTitleFont(42);
   Graph_g_area_basic1027->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_area_basic1027->GetYaxis()->SetLabelFont(42);
   Graph_g_area_basic1027->GetYaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1027->GetYaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1027->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_area_basic1027->GetYaxis()->SetTitleFont(42);
   Graph_g_area_basic1027->GetZaxis()->SetLabelFont(42);
   Graph_g_area_basic1027->GetZaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1027->GetZaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1027->GetZaxis()->SetTitleOffset(1);
   Graph_g_area_basic1027->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_area_basic1027);
   
   gre->Draw("ape");
   
   Double_t Area_fx1028[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Area_fy1028[9] = { 4.765806, 4.31279, 3.662549, 2.973468, 2.431756, 1.975516, 1.603617, 1.326635, 1.153884 };
   Double_t Area_fex1028[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Area_fey1028[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Area_fx1028,Area_fy1028,Area_fex1028,Area_fey1028);
   gre->SetName("Area");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(24);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Area1028 = new TH1F("Graph_Area1028","Graph",100,0,88);
   Graph_Area1028->SetMinimum(0.7926918);
   Graph_Area1028->SetMaximum(5.126998);
   Graph_Area1028->SetDirectory(nullptr);
   Graph_Area1028->SetStats(0);
   Graph_Area1028->SetLineWidth(2);
   Graph_Area1028->SetMarkerStyle(20);
   Graph_Area1028->SetMarkerSize(1.2);
   Graph_Area1028->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Area1028->GetXaxis()->SetLabelFont(42);
   Graph_Area1028->GetXaxis()->SetLabelSize(0.05);
   Graph_Area1028->GetXaxis()->SetTitleSize(0.05);
   Graph_Area1028->GetXaxis()->SetTitleOffset(1.4);
   Graph_Area1028->GetXaxis()->SetTitleFont(42);
   Graph_Area1028->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Area1028->GetYaxis()->SetLabelFont(42);
   Graph_Area1028->GetYaxis()->SetLabelSize(0.05);
   Graph_Area1028->GetYaxis()->SetTitleSize(0.05);
   Graph_Area1028->GetYaxis()->SetTitleOffset(1.4);
   Graph_Area1028->GetYaxis()->SetTitleFont(42);
   Graph_Area1028->GetZaxis()->SetLabelFont(42);
   Graph_Area1028->GetZaxis()->SetLabelSize(0.05);
   Graph_Area1028->GetZaxis()->SetTitleSize(0.05);
   Graph_Area1028->GetZaxis()->SetTitleOffset(1);
   Graph_Area1028->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Area1028);
   
   gre->Draw("pe");
   
   Double_t g_poission_total_fx1029[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_total_fy1029[9] = { 4.962178, 4.512191, 3.857012, 3.145587, 2.567767, 2.085803, 1.696882, 1.400386, 1.199655 };
   Double_t g_poission_total_fex1029[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_total_fey1029[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_total_fx1029,g_poission_total_fy1029,g_poission_total_fex1029,g_poission_total_fey1029);
   gre->SetName("g_poission_total");
   gre->SetTitle("Graph");
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_total1029 = new TH1F("Graph_g_poission_total1029","Graph",100,0,82.25);
   Graph_g_poission_total1029->SetMinimum(0.9);
   Graph_g_poission_total1029->SetMaximum(6.1);
   Graph_g_poission_total1029->SetDirectory(nullptr);
   Graph_g_poission_total1029->SetStats(0);
   Graph_g_poission_total1029->SetLineWidth(2);
   Graph_g_poission_total1029->SetMarkerStyle(20);
   Graph_g_poission_total1029->SetMarkerSize(1.2);
   Graph_g_poission_total1029->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_total1029->GetXaxis()->SetRange(0,98);
   Graph_g_poission_total1029->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_total1029->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1029->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1029->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1029->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_total1029->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_total1029->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_total1029->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1029->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1029->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1029->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_total1029->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_total1029->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1029->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1029->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_total1029->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_total1029);
   
   gre->Draw("l");
   
   Double_t g_poission_v2_star_fx1030[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v2_star_fy1030[9] = { 5.411536, 5.201725, 4.707584, 3.943134, 3.136646, 2.41212, 1.853958, 1.468896, 1.234053 };
   Double_t g_poission_v2_star_fex1030[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v2_star_fey1030[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v2_star_fx1030,g_poission_v2_star_fy1030,g_poission_v2_star_fex1030,g_poission_v2_star_fey1030);
   gre->SetName("g_poission_v2_star");
   gre->SetTitle("Graph");
   gre->SetLineStyle(2);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v2_star1030 = new TH1F("Graph_g_poission_v2_star1030","Graph",100,0,82.25);
   Graph_g_poission_v2_star1030->SetMinimum(0.9);
   Graph_g_poission_v2_star1030->SetMaximum(6.1);
   Graph_g_poission_v2_star1030->SetDirectory(nullptr);
   Graph_g_poission_v2_star1030->SetStats(0);
   Graph_g_poission_v2_star1030->SetLineWidth(2);
   Graph_g_poission_v2_star1030->SetMarkerStyle(20);
   Graph_g_poission_v2_star1030->SetMarkerSize(1.2);
   Graph_g_poission_v2_star1030->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v2_star1030->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v2_star1030->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1030->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1030->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1030->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1030->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1030->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v2_star1030->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1030->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1030->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1030->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1030->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1030->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1030->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1030->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1030->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v2_star1030->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v2_star1030);
   
   gre->Draw("l");
   
   Double_t g_poission_v3_star_fx1031[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v3_star_fy1031[9] = { 5.549673, 5.335771, 4.812453, 4.009034, 3.1759, 2.432295, 1.862233, 1.471324, 1.234846 };
   Double_t g_poission_v3_star_fex1031[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v3_star_fey1031[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v3_star_fx1031,g_poission_v3_star_fy1031,g_poission_v3_star_fex1031,g_poission_v3_star_fey1031);
   gre->SetName("g_poission_v3_star");
   gre->SetTitle("Graph");
   gre->SetLineStyle(10);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v3_star1031 = new TH1F("Graph_g_poission_v3_star1031","Graph",100,0,82.25);
   Graph_g_poission_v3_star1031->SetMinimum(0.9);
   Graph_g_poission_v3_star1031->SetMaximum(6.1);
   Graph_g_poission_v3_star1031->SetDirectory(nullptr);
   Graph_g_poission_v3_star1031->SetStats(0);
   Graph_g_poission_v3_star1031->SetLineWidth(2);
   Graph_g_poission_v3_star1031->SetMarkerStyle(20);
   Graph_g_poission_v3_star1031->SetMarkerSize(1.2);
   Graph_g_poission_v3_star1031->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v3_star1031->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v3_star1031->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1031->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1031->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1031->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1031->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1031->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v3_star1031->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1031->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1031->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1031->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1031->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1031->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1031->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1031->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1031->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v3_star1031->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v3_star1031);
   
   gre->Draw("l");
   
   TLegend *leg = new TLegend(0.18,0.18,0.4,0.33,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("g_area_basic","Basic Cones","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(20);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Area","Randomized #kern[-0.5]{#eta#phi}","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(24);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   leg->Draw();
   
   leg = new TLegend(0.18,0.34,0.4,0.5,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   entry=leg->AddEntry("g_poission_total","#sigma_{P}","l");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(3);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v2_star","#sigma_{P}#kern[0.05]{#oplus}#kern[0.05]{#sigma_{NS}(v_{2})}","l");
   entry->SetLineColor(1);
   entry->SetLineStyle(2);
   entry->SetLineWidth(3);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v3_star","#sigma_{P}#kern[0.05]{#oplus}#kern[0.05]{#sigma_{NS}(v_{2} + v_{3})}","l");
   entry->SetLineColor(1);
   entry->SetLineStyle(10);
   entry->SetLineWidth(3);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   leg->Draw();
   TLatex *   tex = new TLatex(0.45,0.88,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.82,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.76,"#it{Area Method}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
