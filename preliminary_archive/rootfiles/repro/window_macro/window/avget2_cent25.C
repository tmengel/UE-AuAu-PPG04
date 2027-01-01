#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent25()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-31205.56,225.6143,176838.2);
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
   
   Double_t g_avg_et2_cent25_fx1146[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent25_fy1146[8] = { 99.13192, 649.8545, 7018.872, 30725.13, 79826.98, 151305.5, 231564.4, 135168.5 };
   Double_t g_avg_et2_cent25_fex1146[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent25_fey1146[8] = { 0.1739084, 1.426789, 18.23344, 87.86597, 239.1659, 466.6105, 726.113, 429.495 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent25_fx1146,g_avg_et2_cent25_fy1146,g_avg_et2_cent25_fex1146,g_avg_et2_cent25_fey1146);
   gre->SetName("g_avg_et2_cent25");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent251146 = new TH1F("Graph_g_avg_et2_cent251146","Graph",100,0,185.8);
   Graph_g_avg_et2_cent251146->SetMinimum(1);
   Graph_g_avg_et2_cent251146->SetMaximum(166436);
   Graph_g_avg_et2_cent251146->SetDirectory(nullptr);
   Graph_g_avg_et2_cent251146->SetStats(0);
   Graph_g_avg_et2_cent251146->SetLineWidth(2);
   Graph_g_avg_et2_cent251146->SetMarkerStyle(20);
   Graph_g_avg_et2_cent251146->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent251146->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent251146->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent251146->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent251146->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent251146->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent251146->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent251146->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent251146->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent251146->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent251146->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent251146->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent251146->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent251146->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent251146->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent251146->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent251146->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent251146->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent251146->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent251146->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent251146);
   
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
      tex = new TLatex(0.19,0.75,"50-52%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
