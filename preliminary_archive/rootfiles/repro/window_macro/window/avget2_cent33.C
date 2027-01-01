#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent33()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-4982.492,225.6143,28240.79);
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
   
   Double_t g_avg_et2_cent33_fx1154[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent33_fy1154[8] = { 43.02449, 213.2579, 1700.599, 5908.634, 13635.8, 24163.29, 35459.93, 20270.6 };
   Double_t g_avg_et2_cent33_fex1154[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent33_fey1154[8] = { 0.07528609, 0.4739341, 4.934834, 21.28242, 55.40561, 105.8421, 162.6189, 95.79669 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent33_fx1154,g_avg_et2_cent33_fy1154,g_avg_et2_cent33_fex1154,g_avg_et2_cent33_fey1154);
   gre->SetName("g_avg_et2_cent33");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent331154 = new TH1F("Graph_g_avg_et2_cent331154","Graph",100,0,185.8);
   Graph_g_avg_et2_cent331154->SetMinimum(1);
   Graph_g_avg_et2_cent331154->SetMaximum(26579.62);
   Graph_g_avg_et2_cent331154->SetDirectory(nullptr);
   Graph_g_avg_et2_cent331154->SetStats(0);
   Graph_g_avg_et2_cent331154->SetLineWidth(2);
   Graph_g_avg_et2_cent331154->SetMarkerStyle(20);
   Graph_g_avg_et2_cent331154->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent331154->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent331154->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent331154->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent331154->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent331154->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent331154->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent331154->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent331154->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent331154->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent331154->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent331154->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent331154->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent331154->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent331154->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent331154->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent331154->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent331154->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent331154->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent331154->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent331154);
   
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
      tex = new TLatex(0.19,0.75,"66-68%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
