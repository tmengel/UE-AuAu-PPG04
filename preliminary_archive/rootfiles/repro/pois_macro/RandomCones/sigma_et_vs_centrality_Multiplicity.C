#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_et_vs_centrality_Multiplicity()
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
   
   Double_t g_mult_basic_fx1032[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_mult_basic_fy1032[9] = { 5.75128, 5.433805, 4.853599, 4.041672, 3.277644, 2.556041, 1.996717, 1.571788, 1.292638 };
   Double_t g_mult_basic_fex1032[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_mult_basic_fey1032[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   TGraphErrors *gre = new TGraphErrors(9,g_mult_basic_fx1032,g_mult_basic_fy1032,g_mult_basic_fex1032,g_mult_basic_fey1032);
   gre->SetName("g_mult_basic");
   gre->SetTitle("Graph");

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#3366ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(21);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_mult_basic1032 = new TH1F("Graph_g_mult_basic1032","Graph",100,0,88);
   Graph_g_mult_basic1032->SetMinimum(0);
   Graph_g_mult_basic1032->SetMaximum(6.1);
   Graph_g_mult_basic1032->SetDirectory(nullptr);
   Graph_g_mult_basic1032->SetStats(0);
   Graph_g_mult_basic1032->SetLineWidth(2);
   Graph_g_mult_basic1032->SetMarkerStyle(20);
   Graph_g_mult_basic1032->SetMarkerSize(1.2);
   Graph_g_mult_basic1032->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_mult_basic1032->GetXaxis()->SetRange(0,91);
   Graph_g_mult_basic1032->GetXaxis()->SetLabelFont(42);
   Graph_g_mult_basic1032->GetXaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1032->GetXaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1032->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_mult_basic1032->GetXaxis()->SetTitleFont(42);
   Graph_g_mult_basic1032->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_mult_basic1032->GetYaxis()->SetLabelFont(42);
   Graph_g_mult_basic1032->GetYaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1032->GetYaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1032->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_mult_basic1032->GetYaxis()->SetTitleFont(42);
   Graph_g_mult_basic1032->GetZaxis()->SetLabelFont(42);
   Graph_g_mult_basic1032->GetZaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1032->GetZaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1032->GetZaxis()->SetTitleOffset(1);
   Graph_g_mult_basic1032->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_mult_basic1032);
   
   gre->Draw("ape");
   
   Double_t Multiplicity_fx1033[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Multiplicity_fy1033[9] = { 4.958985, 4.477394, 3.765888, 3.028489, 2.457896, 1.987096, 1.608379, 1.332689, 1.170347 };
   Double_t Multiplicity_fex1033[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Multiplicity_fey1033[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Multiplicity_fx1033,Multiplicity_fy1033,Multiplicity_fex1033,Multiplicity_fey1033);
   gre->SetName("Multiplicity");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#3366ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(25);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Multiplicity1033 = new TH1F("Graph_Multiplicity1033","Graph",100,0,88);
   Graph_Multiplicity1033->SetMinimum(0.7914829);
   Graph_Multiplicity1033->SetMaximum(5.337849);
   Graph_Multiplicity1033->SetDirectory(nullptr);
   Graph_Multiplicity1033->SetStats(0);
   Graph_Multiplicity1033->SetLineWidth(2);
   Graph_Multiplicity1033->SetMarkerStyle(20);
   Graph_Multiplicity1033->SetMarkerSize(1.2);
   Graph_Multiplicity1033->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Multiplicity1033->GetXaxis()->SetLabelFont(42);
   Graph_Multiplicity1033->GetXaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1033->GetXaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1033->GetXaxis()->SetTitleOffset(1.4);
   Graph_Multiplicity1033->GetXaxis()->SetTitleFont(42);
   Graph_Multiplicity1033->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Multiplicity1033->GetYaxis()->SetLabelFont(42);
   Graph_Multiplicity1033->GetYaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1033->GetYaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1033->GetYaxis()->SetTitleOffset(1.4);
   Graph_Multiplicity1033->GetYaxis()->SetTitleFont(42);
   Graph_Multiplicity1033->GetZaxis()->SetLabelFont(42);
   Graph_Multiplicity1033->GetZaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1033->GetZaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1033->GetZaxis()->SetTitleOffset(1);
   Graph_Multiplicity1033->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Multiplicity1033);
   
   gre->Draw("pe");
   
   Double_t g_poission_total_fx1034[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_total_fy1034[9] = { 4.962178, 4.512191, 3.857012, 3.145587, 2.567767, 2.085803, 1.696882, 1.400386, 1.199655 };
   Double_t g_poission_total_fex1034[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_total_fey1034[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_total_fx1034,g_poission_total_fy1034,g_poission_total_fex1034,g_poission_total_fey1034);
   gre->SetName("g_poission_total");
   gre->SetTitle("Graph");
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_total1034 = new TH1F("Graph_g_poission_total1034","Graph",100,0,82.25);
   Graph_g_poission_total1034->SetMinimum(0.9);
   Graph_g_poission_total1034->SetMaximum(6.1);
   Graph_g_poission_total1034->SetDirectory(nullptr);
   Graph_g_poission_total1034->SetStats(0);
   Graph_g_poission_total1034->SetLineWidth(2);
   Graph_g_poission_total1034->SetMarkerStyle(20);
   Graph_g_poission_total1034->SetMarkerSize(1.2);
   Graph_g_poission_total1034->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_total1034->GetXaxis()->SetRange(0,98);
   Graph_g_poission_total1034->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_total1034->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1034->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1034->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1034->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_total1034->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_total1034->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_total1034->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1034->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1034->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1034->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_total1034->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_total1034->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1034->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1034->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_total1034->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_total1034);
   
   gre->Draw("l");
   
   Double_t g_poission_v2_star_fx1035[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v2_star_fy1035[9] = { 5.411536, 5.201725, 4.707584, 3.943134, 3.136646, 2.41212, 1.853958, 1.468896, 1.234053 };
   Double_t g_poission_v2_star_fex1035[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v2_star_fey1035[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v2_star_fx1035,g_poission_v2_star_fy1035,g_poission_v2_star_fex1035,g_poission_v2_star_fey1035);
   gre->SetName("g_poission_v2_star");
   gre->SetTitle("Graph");
   gre->SetLineStyle(2);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v2_star1035 = new TH1F("Graph_g_poission_v2_star1035","Graph",100,0,82.25);
   Graph_g_poission_v2_star1035->SetMinimum(0.9);
   Graph_g_poission_v2_star1035->SetMaximum(6.1);
   Graph_g_poission_v2_star1035->SetDirectory(nullptr);
   Graph_g_poission_v2_star1035->SetStats(0);
   Graph_g_poission_v2_star1035->SetLineWidth(2);
   Graph_g_poission_v2_star1035->SetMarkerStyle(20);
   Graph_g_poission_v2_star1035->SetMarkerSize(1.2);
   Graph_g_poission_v2_star1035->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v2_star1035->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v2_star1035->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1035->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1035->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1035->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1035->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1035->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v2_star1035->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1035->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1035->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1035->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1035->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1035->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1035->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1035->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1035->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v2_star1035->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v2_star1035);
   
   gre->Draw("l");
   
   Double_t g_poission_v3_star_fx1036[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v3_star_fy1036[9] = { 5.549673, 5.335771, 4.812453, 4.009034, 3.1759, 2.432295, 1.862233, 1.471324, 1.234846 };
   Double_t g_poission_v3_star_fex1036[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v3_star_fey1036[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v3_star_fx1036,g_poission_v3_star_fy1036,g_poission_v3_star_fex1036,g_poission_v3_star_fey1036);
   gre->SetName("g_poission_v3_star");
   gre->SetTitle("Graph");
   gre->SetLineStyle(10);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v3_star1036 = new TH1F("Graph_g_poission_v3_star1036","Graph",100,0,82.25);
   Graph_g_poission_v3_star1036->SetMinimum(0.9);
   Graph_g_poission_v3_star1036->SetMaximum(6.1);
   Graph_g_poission_v3_star1036->SetDirectory(nullptr);
   Graph_g_poission_v3_star1036->SetStats(0);
   Graph_g_poission_v3_star1036->SetLineWidth(2);
   Graph_g_poission_v3_star1036->SetMarkerStyle(20);
   Graph_g_poission_v3_star1036->SetMarkerSize(1.2);
   Graph_g_poission_v3_star1036->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v3_star1036->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v3_star1036->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1036->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1036->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1036->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1036->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1036->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v3_star1036->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1036->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1036->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1036->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1036->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1036->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1036->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1036->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1036->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v3_star1036->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v3_star1036);
   
   gre->Draw("l");
   
   TLegend *leg = new TLegend(0.18,0.18,0.4,0.33,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("g_mult_basic","Basic Cones","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#3366ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Multiplicity","Randomized #kern[-0.5]{#eta#phi}","p");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#3366ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(25);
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
      tex = new TLatex(0.45,0.76,"#it{Multiplicity Method}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
