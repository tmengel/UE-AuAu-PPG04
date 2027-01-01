#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent18()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-120297.4,225.6143,681691.8);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent18_fx1139[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent18_fy1139[8] = { 222.8994, 1840.642, 23450.01, 112094.6, 302086.6, 583265.8, 902194, 529397.3 };
   Double_t g_avg_et2_cent18_fex1139[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent18_fey1139[8] = { 0.348275, 3.468534, 49.11095, 247.6228, 685.7175, 1349.308, 2111.343, 1252.489 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent18_fx1139,g_avg_et2_cent18_fy1139,g_avg_et2_cent18_fex1139,g_avg_et2_cent18_fey1139);
   gre->SetName("g_avg_et2_cent18");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent181139 = new TH1F("Graph_g_avg_et2_cent181139","Graph",100,0,185.8);
   Graph_g_avg_et2_cent181139->SetMinimum(1);
   Graph_g_avg_et2_cent181139->SetMaximum(641592.3);
   Graph_g_avg_et2_cent181139->SetDirectory(nullptr);
   Graph_g_avg_et2_cent181139->SetStats(0);
   Graph_g_avg_et2_cent181139->SetLineWidth(2);
   Graph_g_avg_et2_cent181139->SetMarkerStyle(20);
   Graph_g_avg_et2_cent181139->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent181139->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent181139->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent181139->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent181139->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent181139->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent181139->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent181139->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent181139->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent181139->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent181139->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent181139->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent181139->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent181139->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent181139->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent181139->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent181139->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent181139->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent181139->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent181139->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent181139);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"36-38%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
