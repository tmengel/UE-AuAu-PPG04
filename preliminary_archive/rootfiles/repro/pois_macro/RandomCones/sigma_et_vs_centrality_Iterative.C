#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_et_vs_centrality_Iterative()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:30:32 2027) by ROOT version 6.32.06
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
   
   Double_t g_sub1_basic_fx1037[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_sub1_basic_fy1037[9] = { 5.511471, 5.186913, 4.632563, 3.866348, 3.09838, 2.432583, 1.892421, 1.469041, 1.187671 };
   Double_t g_sub1_basic_fex1037[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sub1_basic_fey1037[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   TGraphErrors *gre = new TGraphErrors(9,g_sub1_basic_fx1037,g_sub1_basic_fy1037,g_sub1_basic_fex1037,g_sub1_basic_fey1037);
   gre->SetName("g_sub1_basic");
   gre->SetTitle("Graph");

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#009900");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(22);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_sub1_basic1037 = new TH1F("Graph_g_sub1_basic1037","Graph",100,0,88);
   Graph_g_sub1_basic1037->SetMinimum(0);
   Graph_g_sub1_basic1037->SetMaximum(6.1);
   Graph_g_sub1_basic1037->SetDirectory(nullptr);
   Graph_g_sub1_basic1037->SetStats(0);
   Graph_g_sub1_basic1037->SetLineWidth(2);
   Graph_g_sub1_basic1037->SetMarkerStyle(20);
   Graph_g_sub1_basic1037->SetMarkerSize(1.2);
   Graph_g_sub1_basic1037->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_sub1_basic1037->GetXaxis()->SetRange(0,91);
   Graph_g_sub1_basic1037->GetXaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1037->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1037->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1037->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_basic1037->GetXaxis()->SetTitleFont(42);
   Graph_g_sub1_basic1037->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_sub1_basic1037->GetYaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1037->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1037->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1037->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_basic1037->GetYaxis()->SetTitleFont(42);
   Graph_g_sub1_basic1037->GetZaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1037->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1037->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1037->GetZaxis()->SetTitleOffset(1);
   Graph_g_sub1_basic1037->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sub1_basic1037);
   
   gre->Draw("ape");
   
   Double_t Iterative_fx1038[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Iterative_fy1038[9] = { 4.760086, 4.343077, 3.782544, 3.114327, 2.567826, 2.080083, 1.674147, 1.346345, 1.117035 };
   Double_t Iterative_fex1038[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Iterative_fey1038[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Iterative_fx1038,Iterative_fy1038,Iterative_fex1038,Iterative_fey1038);
   gre->SetName("Iterative");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#009900");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(26);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Iterative1038 = new TH1F("Graph_Iterative1038","Graph",100,0,88);
   Graph_Iterative1038->SetMinimum(0.7527301);
   Graph_Iterative1038->SetMaximum(5.124391);
   Graph_Iterative1038->SetDirectory(nullptr);
   Graph_Iterative1038->SetStats(0);
   Graph_Iterative1038->SetLineWidth(2);
   Graph_Iterative1038->SetMarkerStyle(20);
   Graph_Iterative1038->SetMarkerSize(1.2);
   Graph_Iterative1038->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Iterative1038->GetXaxis()->SetLabelFont(42);
   Graph_Iterative1038->GetXaxis()->SetLabelSize(0.05);
   Graph_Iterative1038->GetXaxis()->SetTitleSize(0.05);
   Graph_Iterative1038->GetXaxis()->SetTitleOffset(1.4);
   Graph_Iterative1038->GetXaxis()->SetTitleFont(42);
   Graph_Iterative1038->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Iterative1038->GetYaxis()->SetLabelFont(42);
   Graph_Iterative1038->GetYaxis()->SetLabelSize(0.05);
   Graph_Iterative1038->GetYaxis()->SetTitleSize(0.05);
   Graph_Iterative1038->GetYaxis()->SetTitleOffset(1.4);
   Graph_Iterative1038->GetYaxis()->SetTitleFont(42);
   Graph_Iterative1038->GetZaxis()->SetLabelFont(42);
   Graph_Iterative1038->GetZaxis()->SetLabelSize(0.05);
   Graph_Iterative1038->GetZaxis()->SetTitleSize(0.05);
   Graph_Iterative1038->GetZaxis()->SetTitleOffset(1);
   Graph_Iterative1038->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Iterative1038);
   
   gre->Draw("pe");
   
   Double_t g_poission_total_fx1039[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_total_fy1039[9] = { 4.962178, 4.512191, 3.857012, 3.145587, 2.567767, 2.085803, 1.696882, 1.400386, 1.199655 };
   Double_t g_poission_total_fex1039[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_total_fey1039[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_total_fx1039,g_poission_total_fy1039,g_poission_total_fex1039,g_poission_total_fey1039);
   gre->SetName("g_poission_total");
   gre->SetTitle("Graph");
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_total1039 = new TH1F("Graph_g_poission_total1039","Graph",100,0,82.25);
   Graph_g_poission_total1039->SetMinimum(0.9);
   Graph_g_poission_total1039->SetMaximum(6.1);
   Graph_g_poission_total1039->SetDirectory(nullptr);
   Graph_g_poission_total1039->SetStats(0);
   Graph_g_poission_total1039->SetLineWidth(2);
   Graph_g_poission_total1039->SetMarkerStyle(20);
   Graph_g_poission_total1039->SetMarkerSize(1.2);
   Graph_g_poission_total1039->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_total1039->GetXaxis()->SetRange(0,98);
   Graph_g_poission_total1039->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_total1039->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1039->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1039->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1039->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_total1039->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_total1039->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_total1039->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1039->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1039->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1039->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_total1039->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_total1039->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1039->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1039->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_total1039->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_total1039);
   
   gre->Draw("l");
   
   Double_t g_poission_v2_star_fx1040[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v2_star_fy1040[9] = { 5.411536, 5.201725, 4.707584, 3.943134, 3.136646, 2.41212, 1.853958, 1.468896, 1.234053 };
   Double_t g_poission_v2_star_fex1040[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v2_star_fey1040[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v2_star_fx1040,g_poission_v2_star_fy1040,g_poission_v2_star_fex1040,g_poission_v2_star_fey1040);
   gre->SetName("g_poission_v2_star");
   gre->SetTitle("Graph");
   gre->SetLineStyle(2);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v2_star1040 = new TH1F("Graph_g_poission_v2_star1040","Graph",100,0,82.25);
   Graph_g_poission_v2_star1040->SetMinimum(0.9);
   Graph_g_poission_v2_star1040->SetMaximum(6.1);
   Graph_g_poission_v2_star1040->SetDirectory(nullptr);
   Graph_g_poission_v2_star1040->SetStats(0);
   Graph_g_poission_v2_star1040->SetLineWidth(2);
   Graph_g_poission_v2_star1040->SetMarkerStyle(20);
   Graph_g_poission_v2_star1040->SetMarkerSize(1.2);
   Graph_g_poission_v2_star1040->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v2_star1040->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v2_star1040->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1040->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1040->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1040->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1040->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1040->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v2_star1040->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1040->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1040->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1040->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1040->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1040->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1040->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1040->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1040->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v2_star1040->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v2_star1040);
   
   gre->Draw("l");
   
   Double_t g_poission_v3_star_fx1041[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v3_star_fy1041[9] = { 5.549673, 5.335771, 4.812453, 4.009034, 3.1759, 2.432295, 1.862233, 1.471324, 1.234846 };
   Double_t g_poission_v3_star_fex1041[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v3_star_fey1041[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v3_star_fx1041,g_poission_v3_star_fy1041,g_poission_v3_star_fex1041,g_poission_v3_star_fey1041);
   gre->SetName("g_poission_v3_star");
   gre->SetTitle("Graph");
   gre->SetLineStyle(10);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v3_star1041 = new TH1F("Graph_g_poission_v3_star1041","Graph",100,0,82.25);
   Graph_g_poission_v3_star1041->SetMinimum(0.9);
   Graph_g_poission_v3_star1041->SetMaximum(6.1);
   Graph_g_poission_v3_star1041->SetDirectory(nullptr);
   Graph_g_poission_v3_star1041->SetStats(0);
   Graph_g_poission_v3_star1041->SetLineWidth(2);
   Graph_g_poission_v3_star1041->SetMarkerStyle(20);
   Graph_g_poission_v3_star1041->SetMarkerSize(1.2);
   Graph_g_poission_v3_star1041->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v3_star1041->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v3_star1041->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1041->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1041->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1041->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1041->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1041->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v3_star1041->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1041->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1041->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1041->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1041->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1041->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1041->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1041->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1041->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v3_star1041->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v3_star1041);
   
   gre->Draw("l");
   
   TLegend *leg = new TLegend(0.18,0.18,0.4,0.33,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("g_sub1_basic","Basic Cones","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(22);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Iterative","Randomized #kern[-0.5]{#eta#phi}","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(26);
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
      tex = new TLatex(0.45,0.76,"#it{Iterative Method}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
